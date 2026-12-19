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
drivers and the state it reads, not the whole `HeuristicManager`. No structural item is open.

## MIP layer (`beers/mip`, `beers/forked/mip`)

No structural item is open.

## LP engine and its interface (`beers/lp`, `beers/lp_iface`)

No structural item is open.

## Architecture and library

- **The directory `beers/forked/mip` and the names of the classes of
  HiGHS origin.** The MIP classes of HiGHS origin that Beers changed sit in
  `beers/forked/mip`, together with the Beers cut helpers (`CutSafety`,
  `CutSense`), while the other Beers files of that purpose sit in
  `beers/mip`; the solver object with its options and model type sits in
  `beers/lp_data`, presolve and the postsolve stack in `beers/presolve`.
  Many of their Beers member functions sit in member files named after the
  class (`*Members.cpp` in `beers/mip`, `beers/lp_data` and
  `beers/presolve`). The files of `beers/forked/mip` and `beers/mip` move to
  `beers/bnb`, the member files merge into the class's files or are named
  by concern, and a class
  with a Beers share of 20 % or more drops "Highs" from its name
  (`HighsMipSolver` becomes `BranchAndBound`, `HighsMipSolverData`
  `BranchAndBoundData`, `HighsDomain` `VariableDomain`, and so on). `Highs`
  and the value types (`HighsInt`, `HighsStatus`, `HighsLp`) keep their
  names.
- **One options class.** `beers::core::Options` holds the bilevel solver's
  typed settings and forwards a list of `name=value` settings to
  `HighsOptions`. The typed settings become registered options, and the one
  class is `BeersOptions`.

## Tests (`beers/check`)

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

## Leave alone

The engine core and its factor family, the ratio test, the PADM library,
`ModelBuilder`, the node-relaxation interface header, the heuristic hook, the
branching registries, the split between the changed files in `beers/` and
the unchanged HiGHS files in `third_party/highs`, the user-heuristic API,
`ProbePass`, `AsyncTreeSearch`, `PairRestartCheck`, the split of
the MIP data's Beers members into files by concern (`MipSolverData*.cpp`;
the files follow the directory and class renames above), the display seam, `solver.h`, the test
registration helpers.

The tree search keeps a queued node's warm start only under the default
node relaxation: `HighsSearch::queuedStart` and the kept start of a
child (`beers/mip/SearchMembers.cpp`) ask
`DefaultNodeRelaxation::startTag` for the tag of a start handle, and a
handle of another relaxation gives none, so a foreign relaxation's queued
nodes start without a kept basis. Giving every relaxation a say needs a
call in the node-relaxation interface, an interface change.

The three engine-status-to-result switches (the simplex solver's own engine,
the node route's `fillResult`, the cleanup lane's `answerOf`) differ on
purpose, each by its owner's rules (named at each switch and pinned by
`TestBeersLpRouteHost`), so a shared mapping would remove none of them.

The row-wise matrix (`ARstart_`, `ARindex_`, `ARvalue_`, `getRow`) stays a
set of upstream members of `HighsMipSolverData`: upstream and Beers code in
about 15 files reads them, and `PairValuation` (`beers/mip/PairValuation.h`)
views them. The lambda probe's node routine (`lambdaProbeNode`) reads the solver
through `PairModelView` but changes the node's `HighsDomain`, whose
propagation reaches the MIP data through the domain's solver pointer, so the
probe runs only inside a MIP solve.

The environment switches that tests set reach the `beers` executable in
the tests that use them, so a programmatic seam cannot replace them:
`BEERS_TEST_PADM_LANES_SEQUENTIAL` (`check_deterministic_backend.py`) and
`BEERS_SD_CAPBOUND_MUT` (`beers_synth_sdjoint_capmut0.1`, a mutation test).
Of the per-solve settings (`env_snapshot.h`), the determinism pair
(`BEERS_DETERMINISTIC`, `BEERS_TICKS_PER_SEC`) is the run's work clock, and
`BEERS_COMPL_FBBT_ROUNDS`, `BEERS_DVS_TIME`, `BEERS_LAMBDA_CLEANUP_NONCAND_W`,
`BEERS_PADM_PROBE` and `BEERS_SD_GATE_MIX` are set by tests that run the
executable; `BEERS_NODE_HEUR_DRY_MAX` belongs to the heuristic drivers'
budget rules, and `BEERS_BRANCH_LEVERAGE_FRAC` is also the lever of
`compl_branching_ab.sh`. `TestProbeCapout` reads the probe pass's counters
from `ProbePass::testHooks()`; the sequence of solves behind them exists
only as census lines (`BEERS_LP_PROBE_LOG`), which the test reads, since an
in-memory record would be pass state kept for a test.

The Beers members of the classes of HiGHS origin (issue #453) stay
members: about 5,000 lines of declarations and data members in the class
headers, and some wholly Beers functions in the class's source files. A
state object per class would only separate code by who wrote it and would
touch every access site. `Highs::selectSimplexSolver` stays a member of the
solver object: it builds the simplex solver that `bilevel_simplex_solver`
selects on the object's built-in simplex instance (`ekk_instance_`), and the
test `beers_simplex_interface_access` allows that construction only in the
solver object's source file.

Inside the upstream functions of the MIP layer and of the solver object's
LP solve, these Beers lines stay woven into upstream statements (issue
#453); each is one statement or a condition on one, so a function would
hold a single line or would have to take upstream's statement with it:

- `HighsMipSolver::solvingReport`: the bilevel flag `bl` that the rows
  read; the bilevel status text, the unbounded reason row, the
  complementarity-violation continuation, the guessed-cutoff iterations and
  the heuristics report call, each one statement at the upstream row it
  changes or follows; the preparation time added to upstream's -V Timing
  line, one term of that line.
- `HighsMipSolverData::printDisplayLine`: the tree-view branch, which
  encloses upstream's two row prints; the root-phase suppression, whose
  body is upstream's logging callback followed by a return, so only the
  condition is Beers; the complementarity header strings, arguments of
  upstream's header format; the tree snapshot call, one statement.
- `HighsMipSolverData::runSetup`: single statements between upstream
  statements (the user-solution node cadence, the deferred node queries,
  the leverage pairs, the candidate one-opt setup, the probe's improving
  bound, the pair lineage, the fractional-fixing trace, the debug
  solution's domain registration); the bilevel term of upstream's
  `detectSymmetries` statement.
- `HighsMipSolverData::queryExternalSolution`: the hook-or-callback
  dispatch with the root lambda overlay, which is upstream's
  `use_callback` condition rewritten into three flags that the rest of the
  function reads.
- `HighsMipSolverData::performRestart`: the cut removal, which is
  upstream's statement placed after the re-presolve and before the root
  finalization; the guessed-cutoff request, the display flag, the probe's
  improving bound and the plain-LP point, one statement each.
- `HighsSearch::evaluateNode`: the node profile's flag and its timers
  around upstream's propagation, pre-LP, flush, LP solve, commit and
  reduced-cost steps, each wrapped around one upstream statement; the
  lambda-probe flags (`lprobe`, `lprobe_reeval`) and the rejected-leaf
  state reset with its tight-retry read, locals that later steps read; the
  upper-limit assertion, the parent observation flag and the tight-retry
  condition on upstream's pseudocost observation, conditions on upstream
  statements.
- `HighsSearch::branch`: the worker and the work tally of the fresh LP,
  two statements on upstream's LP copy.
- `HighsDomain::markPropagateUnqueued`: the node-local row bounds read in
  place of the model's, two operands of upstream's statements.
- `HighsNodeQueue::placeNode`: the node's start and the node-path size,
  two statements.
- `HighsMipWorker::lowerLimits`: the publication of the limits to the
  asynchronous tree, one statement.
- `HighsMipSolver::runRootRestartPhase`: the root evaluation window
  (`root_eval_active_` set and cleared around upstream's
  `evaluateRootNode`), two statements on one upstream statement; the calls
  of the root phase's Beers steps (`rootTimingBaseline`, `noteRootEndWork`,
  `logRootHandover`) and of the [root-timing] block, one statement each.
- `HighsMipSolver::finalizeModelStatus`: the dual bound of an unbounded
  bilevel relaxation, one statement after upstream's bound statements, and
  of an infeasible bilevel verdict, one statement after upstream's status
  decision at the end of the function; the complementarity failure in
  upstream's status decision, a branch of upstream's condition and an
  `else if` on it; the calls of the bilevel status rules
  (`withdrawUnacceptedPairOptimum`, `markIncompleteSearch`).
- `HighsMipSolverData::runRootHeuristicsPass`: the complementarity LNS
  ladder, one call of `runComplementarityLnsLadder` with its exit; the
  heuristics-report scopes (`StockHeuristicScope`), each around one upstream
  heuristic call. The external-solution queries are upstream's.
- `HighsMipSolverData::rootSeparationLoopStep`: the `restartAllowed` term
  of upstream's restart exit; the cut-pool count before the round, a local
  that the template-only round exit reads; the heuristics-report scope
  around upstream's central rounding; the calls of the round's Beers steps
  (`templateOnlyRoundAddedNoCut`, `countRootBoundStall`,
  `traceRootSeparationRound`, `rootCutLaneTailedOff`), one statement each.
- `Highs::callSolveLp`: the simplex solver selection before upstream's
  solver object (`selectSimplexSolver`) and the simplex solver among the
  object's arguments; the solve kind and the IPM basis cleanup, one
  assignment each to the object; the busy mark (`SimplexBusy`) around
  upstream's `solveLp`; the IPX work added to the solver's total, one
  statement.
