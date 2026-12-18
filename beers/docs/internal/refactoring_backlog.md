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

No structural item is open.

## Architecture and library

- **The environment check and the snapshot sit in `beers/core`, their
  callers below it.** `beers_env_validated` (`beers/util/env_flag.hpp`),
  `env_snapshot` and `env_snapshot_of_solve` (`beers/util/env_snapshot.h`)
  are defined in `beers/core/env_settings.cpp`, next to the entry checks'
  count and the snapshot that `EnvironmentCheck` keeps and the table of the
  `BEERS_*` variables that `read_env_snapshot` reads (the exceptions of the
  util-body rule of `check_layers.py`), and the solver object's library
  entries (`beers/forked/lp_data/Highs.cpp`, `HighsInterface.cpp`) include
  `beers/core/env_settings.h` for the check (two known exceptions). Moving
  the snapshot and the check below the kernel moves the table with them;
  its check of a dump selection reads `beers/lp_iface`.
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

- **`BEERS_FACE_CANON_ITERS` exists for one test.** The face LP's iteration
  cap (default 20000, `LpRelaxationFace.cpp`) is set to 0 only by
  `beers_face_iteration_fallback`, a library test program in its own
  process. A fixed constant needs a cap through the face-point call
  (`ComplementarityBranching.cpp` to `HighsLpRelaxation::faceCanonicalPoint`)
  or a process-wide test hook, and the name joins the retired names
  (`feature_controls.cpp`).
- **`BEERS_TEST_PADM_NODE_FREQ` exists for three checkers.** It is read
  only in `beers/app/command_line.cpp`, which hands it to the solve as
  `Options::padm_node_freq`, the programmatic seam. Retiring the name means
  rewriting `check_node_padm_budget.py`, `check_feature_controls.py` and
  `check_node_hook_parallel.py`, which set it on runs of the executable, as
  library test programs that set the option.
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
- **`TestBeersLpDualSimplex.cpp` is one file of about 6,000 lines.** Its
  parts (hand, soundness, random, cost edits, limits, row events, column
  edits) share helpers defined inside the parts (the random part's
  `RandomLp`, `RandomStats`, `randomEdits`, `checkResult`, `statesEqual`
  serve the row and column parts), and `main` calls about 50 test
  functions from one anonymous namespace; a split moves those helpers into
  a support header and the test functions out of the anonymous namespace.

## Leave alone

The engine core and its factor family, the ratio test, the PADM library,
`ModelBuilder`, the node-relaxation interface header, the heuristic hook, the
branching registries, the forked/pristine split, the user-heuristic API,
`ProbePass`, `AsyncTreeSearch`, `PairRestartCheck`, the member-file split of
the MIP data, the display seam, `solver.h`, the test registration helpers.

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
